// Step 4: Reconstruct time with timeline correction (slope * (run - ref_run))
// Adapted from validation.cc — outputs ROOT files with same branch structure as input

#include "atof_constants.h"
#include "atof_time.h"

#include <TFile.h>
#include <TTree.h>

#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include <filesystem>

namespace fs = std::filesystem;

static const std::string INPUT_DIR   = "/Volumes/Store/ALERT/ifarm/tree/calibration/elastic-tree-v10";
static const std::string CCDB_BASE   = "/Users/zhiwanxu/Documents/Work/timeline-constants-new/upload";
static const std::string UPD_DIR     = "upd-ccdb";
static const std::string OUTPUT_DIR  = "output/reconstruction";

struct BarTDCHit { double tdc, tot; };

static int extractRunNumber(const std::string& filename) {
    auto pos = filename.find("data_");
    if (pos == std::string::npos) return -1;
    return std::stoi(filename.substr(pos + 5));
}

static std::vector<std::string> findRunFiles(const std::string& dir, int startRun, int stopRun) {
    std::vector<std::string> files;
    for (auto& entry : fs::directory_iterator(dir)) {
        std::string name = entry.path().filename().string();
        if (name.find("data_") == 0 && name.find("_0_9.root") != std::string::npos) {
            int rn = extractRunNumber(name);
            if (rn >= startRun && rn <= stopRun)
                files.push_back(entry.path().string());
        }
    }
    std::sort(files.begin(), files.end());
    return files;
}

static void processRun(const std::string& inputFile, const ConstantsLoader& constants, int runNumber) {
    TFile* fin = TFile::Open(inputFile.c_str(), "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "Cannot open " << inputFile << std::endl;
        return;
    }
    TTree* tree = (TTree*)fin->Get("HIT");
    if (!tree) {
        std::cerr << "No HIT tree in " << inputFile << std::endl;
        fin->Close(); return;
    }

    // Check TDC branches exist
    if (!tree->GetBranch("tdc_sector")) {
        std::cerr << "WARNING: run " << runNumber << " missing TDC branches, skipping" << std::endl;
        fin->Close(); return;
    }

    // Input branches
    int EventID;
    double starttime;
    std::vector<int>    *sector = nullptr, *layer = nullptr, *component = nullptr;
    std::vector<double> *time_v = nullptr, *bar_z = nullptr;
    std::vector<int>    *tdc_sector = nullptr, *tdc_layer = nullptr;
    std::vector<int>    *tdc_component = nullptr, *tdc_order = nullptr;
    std::vector<double> *tdc = nullptr, *tot = nullptr;
    std::vector<float>  *electron = nullptr;

    tree->SetBranchAddress("EventID",       &EventID);
    tree->SetBranchAddress("starttime",     &starttime);
    tree->SetBranchAddress("sector",        &sector);
    tree->SetBranchAddress("layer",         &layer);
    tree->SetBranchAddress("component",     &component);
    tree->SetBranchAddress("time",          &time_v);
    tree->SetBranchAddress("bar_z",         &bar_z);
    tree->SetBranchAddress("tdc_sector",    &tdc_sector);
    tree->SetBranchAddress("tdc_layer",     &tdc_layer);
    tree->SetBranchAddress("tdc_component", &tdc_component);
    tree->SetBranchAddress("tdc_order",     &tdc_order);
    tree->SetBranchAddress("tdc",           &tdc);
    tree->SetBranchAddress("tot",           &tot);
    if (tree->GetBranch("electron"))
        tree->SetBranchAddress("electron",  &electron);

    // Output file — same branch structure as input
    std::string outName = OUTPUT_DIR + "/data_" + std::to_string(runNumber) + "_0_9_new.root";
    TFile* fout = new TFile(outName.c_str(), "RECREATE");
    TTree* outTree = new TTree("HIT", "HIT");

    int out_EventID, out_Event;
    double out_starttime;
    std::vector<int>    out_sector, out_layer, out_component;
    std::vector<double> out_time, out_bar_z;
    std::vector<int>    out_tdc_sector, out_tdc_layer, out_tdc_component, out_tdc_order;
    std::vector<double> out_tdc, out_tot;
    std::vector<float>  out_electron;

    outTree->Branch("EventID",       &out_EventID);
    outTree->Branch("Event",         &out_Event);
    outTree->Branch("starttime",     &out_starttime);
    outTree->Branch("electron",      &out_electron);
    outTree->Branch("sector",        &out_sector);
    outTree->Branch("layer",         &out_layer);
    outTree->Branch("component",     &out_component);
    outTree->Branch("time",          &out_time);
    outTree->Branch("bar_z",         &out_bar_z);
    outTree->Branch("tdc_sector",    &out_tdc_sector);
    outTree->Branch("tdc_layer",     &out_tdc_layer);
    outTree->Branch("tdc_component", &out_tdc_component);
    outTree->Branch("tdc_order",     &out_tdc_order);
    outTree->Branch("tdc",           &out_tdc);
    outTree->Branch("tot",           &out_tot);

    // Also read Event branch if it exists
    int Event = 0;
    if (tree->GetBranch("Event")) tree->SetBranchAddress("Event", &Event);

    long long nEvents = tree->GetEntries();
    std::cout << "  Processing " << nEvents << " events..." << std::endl;

    for (long long iEvt = 0; iEvt < nEvents; iEvt++) {
        tree->GetEntry(iEvt);

        if (iEvt % 100000 == 0 && iEvt > 0)
            std::cout << "    Event " << iEvt << "/" << nEvents << std::endl;

        // Copy event-level info
        out_EventID   = EventID;
        out_Event     = Event;
        out_starttime = starttime;
        out_electron  = electron ? *electron : std::vector<float>{};

        // Copy TDC branches unchanged
        out_tdc_sector    = *tdc_sector;
        out_tdc_layer     = *tdc_layer;
        out_tdc_component = *tdc_component;
        out_tdc_order     = *tdc_order;
        out_tdc           = *tdc;
        out_tot           = *tot;

        // Reconstruct time for each reco hit
        out_sector.clear();
        out_layer.clear();
        out_component.clear();
        out_time.clear();
        out_bar_z.clear();

        // Build TDC lookup for this event
        // Wedges: key = s*1000+l*100+c -> (tdc_value)
        // Bars: grouped by s*10+l -> order 0/1 lists
        std::map<int, double> wedgeTDC;  // key -> tdc value (first match)
        std::map<int, std::vector<BarTDCHit>> barDown, barUp;

        for (size_t i = 0; i < tdc_sector->size(); i++) {
            int s = (*tdc_sector)[i], l = (*tdc_layer)[i];
            int c = (*tdc_component)[i], o = (*tdc_order)[i];

            if (c < 10) {
                int key = s * 1000 + l * 100 + c;
                if (wedgeTDC.find(key) == wedgeTDC.end())
                    wedgeTDC[key] = (*tdc)[i];
            } else {
                int key = s * 10 + l;
                BarTDCHit hit{(*tdc)[i], (*tot)[i]};
                if (o == 0) barDown[key].push_back(hit);
                else        barUp[key].push_back(hit);
            }
        }

        // Process each reco hit from input — reconstruct with correction
        for (size_t i = 0; i < sector->size(); i++) {
            int s = (*sector)[i], l = (*layer)[i], c = (*component)[i];

            out_sector.push_back(s);
            out_layer.push_back(l);
            out_component.push_back(c);

            TimeOffset offset = constants.getTimeOffset(s, l, c);
            double dt = (runNumber - offset.ref_run) * offset.slope;

            if (c < 10) {
                // Wedge: reconstruct from TDC with correction
                int key = s * 1000 + l * 100 + c;
                auto it = wedgeTDC.find(key);
                if (it != wedgeTDC.end()) {
                    out_time.push_back(wedgeTime(it->second, starttime, offset, dt));
                } else {
                    out_time.push_back((*time_v)[i]);  // fallback to original
                }
                out_bar_z.push_back((i < bar_z->size()) ? (*bar_z)[i] : 0.0);
            } else {
                // Bar: find matching pair and compute corrected time
                int slKey = s * 10 + l;
                auto itD = barDown.find(slKey);
                auto itU = barUp.find(slKey);

                double timeShift = (starttime < 0) ? ATOFParam::FT_TIME_SHIFT : 0.0;
                double veff_ccdb = constants.getVeff(s, l);
                bool found = false;

                if (itD != barDown.end() && itU != barUp.end()) {
                    double bestDiff = 1e9;
                    double bestTime = 0, bestZ = 0;
                    for (auto& dHit : itD->second) {
                        double tDown = barDownTime(dHit.tdc, starttime, offset, dt);
                        for (auto& uHit : itU->second) {
                            double tUp = barUpTime(uHit.tdc, starttime, offset, dt);
                            if (std::abs(tUp + tDown - timeShift) >= ATOFParam::BAR_TIME_WINDOW)
                                continue;
                            double bTime = barTime(tUp, tDown, uHit.tot, dHit.tot, veff_ccdb);
                            double bZ = barZ(tUp, tDown, veff_ccdb);
                            // Match to original time to find the right pair
                            double diff = std::abs(bTime - (*time_v)[i]);
                            if (diff < bestDiff) {
                                bestDiff = diff;
                                bestTime = bTime;
                                bestZ = bZ;
                                found = true;
                            }
                        }
                    }
                    if (found) {
                        out_time.push_back(bestTime);
                        out_bar_z.push_back(bestZ);
                    }
                }
                if (!found) {
                    out_time.push_back((*time_v)[i]);  // fallback
                    out_bar_z.push_back((i < bar_z->size()) ? (*bar_z)[i] : 0.0);
                }
            }
        }

        outTree->Fill();
    }

    outTree->Write();
    fout->Close();
    fin->Close();
    std::cout << "  Saved: " << outName << std::endl;
}

int main(int argc, char* argv[]) {
    int startRun = 0, stopRun = 99999;
    std::vector<int> splitRuns;  // breakpoints between sub-periods
    int periodStart = -1, periodEnd = -1;
    std::string inputDir = INPUT_DIR;

    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--start-run" && i + 1 < argc) startRun = std::stoi(argv[++i]);
        else if (arg == "--stop-run" && i + 1 < argc) stopRun = std::stoi(argv[++i]);
        else if (arg == "--split-run") {
            // Accept multiple values: --split-run 22410 22475
            while (i + 1 < argc && argv[i+1][0] != '-') {
                splitRuns.push_back(std::stoi(argv[++i]));
            }
        }
        else if (arg == "--period-start" && i + 1 < argc) periodStart = std::stoi(argv[++i]);
        else if (arg == "--period-end" && i + 1 < argc) periodEnd = std::stoi(argv[++i]);
        else if (arg == "--input-dir" && i + 1 < argc) inputDir = argv[++i];
    }

    if (periodStart < 0) periodStart = startRun;
    if (periodEnd < 0) periodEnd = stopRun;

    // Sort split points and build sub-period boundaries
    // E.g. periodStart=22359, splitRuns={22410,22475}, periodEnd=22693
    // -> sub-periods: [22359,22409], [22410,22474], [22475,22693]
    std::sort(splitRuns.begin(), splitRuns.end());

    struct SubPeriod { int start, end; };
    std::vector<SubPeriod> subPeriods;

    if (splitRuns.empty()) {
        // No split — will use normal loadUpdated
    } else {
        int prev = periodStart;
        for (int sp : splitRuns) {
            subPeriods.push_back({prev, sp - 1});
            prev = sp;
        }
        subPeriods.push_back({prev, periodEnd});

        std::cout << "Split-run mode: " << splitRuns.size() << " breakpoint(s)" << std::endl;
        for (size_t i = 0; i < subPeriods.size(); i++) {
            std::cout << "  Sub-period " << (i+1) << ": "
                      << subPeriods[i].start << "-" << subPeriods[i].end << std::endl;
        }
    }

    fs::create_directories(OUTPUT_DIR);

    auto runFiles = findRunFiles(inputDir, startRun, stopRun);
    if (runFiles.empty()) {
        std::cerr << "No run files in range [" << startRun << ", " << stopRun << "]" << std::endl;
        return 1;
    }
    std::cout << "Found " << runFiles.size() << " run files" << std::endl;

    std::vector<std::string> skipped;

    for (auto& file : runFiles) {
        int runNumber = extractRunNumber(file);
        std::cout << "\nRun " << runNumber << ": " << file << std::endl;

        // Load updated constants
        ConstantsLoader constants;
        bool loaded = false;

        if (!subPeriods.empty()) {
            // Split mode: find which sub-period this run belongs to
            for (auto& sp : subPeriods) {
                if (runNumber >= sp.start && runNumber <= sp.end) {
                    loaded = constants.loadUpdatedSplit(runNumber, CCDB_BASE, UPD_DIR,
                                                        sp.start, sp.end);
                    break;
                }
            }
        } else {
            // Normal mode: single period
            loaded = constants.loadUpdated(runNumber, CCDB_BASE, UPD_DIR);
        }

        if (!loaded) {
            std::cerr << "  Failed to load constants, skipping" << std::endl;
            skipped.push_back(file);
            continue;
        }

        processRun(file, constants, runNumber);
    }

    if (!skipped.empty()) {
        std::cout << "\n=== Skipped Runs (" << skipped.size() << ") ===" << std::endl;
        for (auto& s : skipped) std::cout << "  " << s << std::endl;
    }
    std::cout << "\nReconstruction done. Processed " << (runFiles.size() - skipped.size())
              << " runs, " << skipped.size() << " skipped." << std::endl;

    // Run timeline QA on the reconstructed output
    std::cout << "\n=== Running timeline QA on reconstructed files ===" << std::endl;
    std::string cmd = "./build/timeline --batch"
                      " --input-dir " + OUTPUT_DIR +
                      " --plot-dir plots/reconstruction"
                      " --output-dir output/reconstruction-timeline"
                      " --fit-dir output/reconstruction-fitting"
                      " --start-run " + std::to_string(startRun) +
                      " --stop-run " + std::to_string(stopRun);
    std::cout << "  Command: " << cmd << std::endl;
    int ret = system(cmd.c_str());
    if (ret != 0) std::cerr << "  Timeline QA returned non-zero status: " << ret << std::endl;

    return 0;
}
