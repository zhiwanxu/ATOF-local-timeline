#ifndef ATOF_CONSTANTS_H
#define ATOF_CONSTANTS_H

#include <string>
#include <map>
#include <vector>

// Physical constants matching Java reconstruction (Parameters.java)
namespace ATOFParam {
    constexpr double TDC2TIME        = 0.015625;   // ns per TDC channel (1/64)
    constexpr double VEFF            = 200.0;       // mm/ns default propagation velocity
    constexpr double WEDGE_THICKNESS = 20.0;        // mm
    constexpr double BAR_THICKNESS   = 3.0;         // mm
    constexpr double LENGTH_ATOF     = 279.7;       // mm total bar length
    constexpr double ATT_L           = 1600.0;      // mm attenuation length
    constexpr double BAR_TIME_WINDOW = 40.0;        // ns bar matching cut
    constexpr double FT_TIME_SHIFT   = 2180.0;      // ns for FT electron events
}

struct TimeOffset {
    double t0      = 0.0;  // global time offset
    double tud     = 0.0;  // bar up-down differential offset
    double slope   = 0.0;  // timeline slope (ns/run) from step3
    double ref_run = 0.0;  // reference run number for timeline correction
};

struct VeffEntry {
    double veff = ATOFParam::VEFF;  // effective velocity (mm/ns)
};

class ConstantsLoader {
public:
    bool load(int runNumber, const std::string& baseDir);

    // Load from updated constants directory (upd-ccdb/) with slope+ref_run in last 2 cols
    bool loadUpdated(int runNumber, const std::string& baseDir, const std::string& updatedDir);

    // Load from updated constants with explicit sub-period range (for split-run)
    // Looks for: updatedDir/constant_time_offsets_{subStart}_{subEnd}_updated.txt
    bool loadUpdatedSplit(int runNumber, const std::string& baseDir,
                          const std::string& updatedDir, int subStart, int subEnd);

    TimeOffset getTimeOffset(int sector, int layer, int component) const;
    double     getVeff(int sector, int layer) const;

    // Run period lookup: returns "XXXXX-YYYYY" string for constants directory
    static std::string getRunRange(int runNumber);

private:
    void loadTimeOffsets(const std::string& filename);
    void loadVeff(const std::string& filename);

    static int makeKey(int sector, int layer, int component) {
        return sector * 1000 + layer * 100 + component;
    }

    std::map<int, TimeOffset> time_offsets_;
    std::map<int, VeffEntry>  veff_;
};

#endif
