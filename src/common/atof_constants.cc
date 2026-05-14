#include "atof_constants.h"
#include <fstream>
#include <sstream>
#include <iostream>

// Run period table: {run_start, run_end, "const_range"}
struct RunPeriod {
    int start, end;
    std::string constRange;
};

static const std::vector<RunPeriod> RUN_PERIODS = {
    {21310, 21435, "21346-21357"},
    {21436, 21611, "21520-21602"},
    {21612, 21978, "21649-21731"},
    {21980, 22204, "22006-22060"},
    {22205, 22358, "22231-22276"},
    {22359, 22693, "22541-22610"},
    {22694, 22708, "22697-22708"},
    {22709, 22791, "22778-22791"},
    {22792, 22980, "22795-22804"},
    {22981, 23015, "23011-23015"},
    {23016, 23065, "23028-23056"},
};

std::string ConstantsLoader::getRunRange(int runNumber) {
    for (const auto& rp : RUN_PERIODS) {
        if (runNumber >= rp.start && runNumber <= rp.end)
            return rp.constRange;
    }
    std::cerr << "WARNING: run " << runNumber << " not in any known period" << std::endl;
    return "";
}

bool ConstantsLoader::load(int runNumber, const std::string& baseDir) {
    std::string range = getRunRange(runNumber);
    if (range.empty()) return false;

    std::string dir = baseDir + "/constants-" + range + "/";
    std::string offsetFile = dir + "constant_time_offsets_run" + range + ".txt";
    std::string veffFile   = dir + "constant_veff_run" + range + ".txt";

    std::cout << "Loading constants for run " << runNumber
              << " from range " << range << std::endl;

    loadTimeOffsets(offsetFile);
    loadVeff(veffFile);

    std::cout << "  Time offsets loaded: " << time_offsets_.size() << " entries" << std::endl;
    std::cout << "  Veff loaded: " << veff_.size() << " entries" << std::endl;
    return true;
}

bool ConstantsLoader::loadUpdated(int runNumber, const std::string& baseDir, const std::string& updatedDir) {
    std::string range = getRunRange(runNumber);
    if (range.empty()) return false;

    // Load veff from original CCDB
    std::string veffFile = baseDir + "/constants-" + range + "/constant_veff_run" + range + ".txt";
    loadVeff(veffFile);

    // Load time offsets from updated directory (has slope+ref_run in last 2 cols)
    std::string offsetFile = updatedDir + "/constant_time_offsets_run" + range + "_updated.txt";
    std::cout << "Loading updated constants for run " << runNumber
              << " from " << offsetFile << std::endl;
    loadTimeOffsets(offsetFile);

    std::cout << "  Time offsets loaded: " << time_offsets_.size() << " entries" << std::endl;
    std::cout << "  Veff loaded: " << veff_.size() << " entries" << std::endl;
    return true;
}

bool ConstantsLoader::loadUpdatedSplit(int runNumber, const std::string& baseDir,
                                       const std::string& updatedDir, int subStart, int subEnd) {
    std::string range = getRunRange(runNumber);
    if (range.empty()) return false;

    // Load veff from original CCDB
    std::string veffFile = baseDir + "/constants-" + range + "/constant_veff_run" + range + ".txt";
    loadVeff(veffFile);

    // Load time offsets from split sub-period file
    std::string offsetFile = updatedDir + "/constant_time_offsets_"
                           + std::to_string(subStart) + "_" + std::to_string(subEnd) + "_updated.txt";
    std::cout << "Loading split constants for run " << runNumber
              << " from " << offsetFile << std::endl;
    loadTimeOffsets(offsetFile);

    std::cout << "  Time offsets loaded: " << time_offsets_.size() << " entries" << std::endl;
    std::cout << "  Veff loaded: " << veff_.size() << " entries" << std::endl;
    return true;
}

void ConstantsLoader::loadTimeOffsets(const std::string& filename) {
    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cerr << "ERROR: cannot open " << filename << std::endl;
        return;
    }

    time_offsets_.clear();
    int sector, layer, component, order;
    double v1, v2, v3, v4, v5;

    while (fin >> sector >> layer >> component >> order >> v1 >> v2 >> v3 >> v4 >> v5) {
        // v1 = t0, v2 = tud, v3 = tw (unused), v4 = slope, v5 = ref_run
        int key = makeKey(sector, layer, component);
        if (time_offsets_.find(key) == time_offsets_.end()) {
            TimeOffset to;
            to.t0      = v1;
            to.tud     = v2;
            to.slope   = v4;
            to.ref_run = v5;
            time_offsets_[key] = to;
        }
    }
}

void ConstantsLoader::loadVeff(const std::string& filename) {
    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cerr << "ERROR: cannot open " << filename << std::endl;
        return;
    }

    veff_.clear();
    int sector, layer, component;
    double v1, v2, v3, v4;

    while (fin >> sector >> layer >> component >> v1 >> v2 >> v3 >> v4) {
        if (component == 10 && v1 > 0) {
            int key = makeKey(sector, layer, component);
            VeffEntry ve;
            ve.veff = v1;
            veff_[key] = ve;
        }
    }
}

TimeOffset ConstantsLoader::getTimeOffset(int sector, int layer, int component) const {
    int key = makeKey(sector, layer, component);
    auto it = time_offsets_.find(key);
    if (it != time_offsets_.end()) return it->second;
    // Fallback: return zero offsets
    return TimeOffset{};
}

double ConstantsLoader::getVeff(int sector, int layer) const {
    int key = makeKey(sector, layer, 10);  // veff is per-bar (component=10)
    auto it = veff_.find(key);
    if (it != veff_.end()) return it->second.veff;
    return ATOFParam::VEFF;  // fallback to default
}
