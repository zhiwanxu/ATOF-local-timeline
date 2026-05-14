#include "atof_constants.h"
#include "atof_time.h"

#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLine.h>
#include <TStyle.h>
#include <TDirectory.h>
#include <TPDF.h>
#include <TLatex.h>

#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <cmath>
#include <tuple>
#include <algorithm>

static const std::string CCDB_BASE = "/Users/zhiwanxu/Documents/Work/timeline-constants-new/upload";

// Extract run number from filename like "data_22083_0_9.root"
int extractRunNumber(const std::string& filename) {
    // Find "data_" then read the number
    auto pos = filename.find("data_");
    if (pos == std::string::npos) return -1;
    return std::stoi(filename.substr(pos + 5));
}

// Key for grouping bar TDC hits by (sector, layer)
struct BarTDCHit {
    double tdc, tot;
};

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <input.root> [output_dir]" << std::endl;
        return 1;
    }

    std::string inputFile = argv[1];
    std::string plotDir   = "plots/validation";
    std::string outputDir = "output/validation";

    // Extract run number
    int runNumber = extractRunNumber(inputFile);
    if (runNumber < 0) {
        std::cerr << "Cannot extract run number from " << inputFile << std::endl;
        return 1;
    }
    std::cout << "Processing run " << runNumber << std::endl;

    // Load calibration constants
    ConstantsLoader constants;
    if (!constants.load(runNumber, CCDB_BASE)) {
        std::cerr << "Failed to load constants for run " << runNumber << std::endl;
        return 1;
    }

    // Open input ROOT file
    TFile* fin = TFile::Open(inputFile.c_str(), "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "Cannot open " << inputFile << std::endl;
        return 1;
    }
    TTree* tree = (TTree*)fin->Get("HIT");
    if (!tree) {
        std::cerr << "Tree 'HIT' not found" << std::endl;
        return 1;
    }

    // Set up input branches
    int EventID;
    double starttime;
    std::vector<int>    *sector = nullptr, *layer = nullptr, *component = nullptr;
    std::vector<double> *time_v = nullptr, *bar_z = nullptr;
    std::vector<int>    *tdc_sector = nullptr, *tdc_layer = nullptr;
    std::vector<int>    *tdc_component = nullptr, *tdc_order = nullptr;
    std::vector<double> *tdc = nullptr, *tot = nullptr;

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

    // Create output file
    std::string outName = outputDir + "/atof_time_" + std::to_string(runNumber) + ".root";
    TFile* fout = new TFile(outName.c_str(), "RECREATE");

    // Output tree: computed times matched with reco
    TTree* outTree = new TTree("computed_hits", "Computed ATOF times");
    int out_EventID;
    double out_starttime;
    std::vector<int>    out_sector, out_layer, out_component;
    std::vector<double> out_computed_time, out_reco_time, out_bar_z;

    outTree->Branch("EventID",       &out_EventID);
    outTree->Branch("starttime",     &out_starttime);
    outTree->Branch("sector",        &out_sector);
    outTree->Branch("layer",         &out_layer);
    outTree->Branch("component",     &out_component);
    outTree->Branch("computed_time", &out_computed_time);
    outTree->Branch("reco_time",     &out_reco_time);
    outTree->Branch("bar_z",         &out_bar_z);

    // Summary histograms
    TH1D* h_res_wedge = new TH1D("h_res_wedge", "Residual (computed - reco) Wedges;#Delta t (ns);Entries",
                                  1000, -1.0, 1.0);
    TH1D* h_res_bar   = new TH1D("h_res_bar",   "Residual (computed - reco) Bars;#Delta t (ns);Entries",
                                  1000, -1.0, 1.0);
    TH2D* h_corr_wedge = new TH2D("h_corr_wedge", "Correlation Wedges;Reco time (ns);Computed time (ns)",
                                    600, -300, 300, 600, -300, 300);
    TH2D* h_corr_bar   = new TH2D("h_corr_bar",   "Correlation Bars;Reco time (ns);Computed time (ns)",
                                    600, -300, 300, 600, -300, 300);

    // Per (sector, layer, component) residual histograms — created on demand
    std::map<int, TH1D*> h_res_slc;
    auto getResHist = [&](int s, int l, int c) -> TH1D* {
        int key = s * 1000 + l * 100 + c;
        auto it = h_res_slc.find(key);
        if (it != h_res_slc.end()) return it->second;
        std::string name = "h_res_s" + std::to_string(s) + "_l" + std::to_string(l) + "_c" + std::to_string(c);
        std::string title = "Residual s" + std::to_string(s) + " l" + std::to_string(l) + " c" + std::to_string(c)
                            + ";#Delta t (ns);Entries";
        TH1D* h = new TH1D(name.c_str(), title.c_str(), 1000, -1.0, 1.0);
        h_res_slc[key] = h;
        return h;
    };

    // Counters
    long long nWedgeMatched = 0, nBarMatched = 0;
    long long nWedgeUnmatched = 0, nBarUnmatched = 0;
    long long nEvents = tree->GetEntries();

    std::cout << "Processing " << nEvents << " events..." << std::endl;

    for (long long iEvt = 0; iEvt < nEvents; iEvt++) {
        tree->GetEntry(iEvt);

        if (iEvt % 100000 == 0)
            std::cout << "  Event " << iEvt << "/" << nEvents << std::endl;

        // Skip empty events
        if (tdc_sector->size() == 0) continue;

        // Clear output vectors
        out_EventID = EventID;
        out_starttime = starttime;
        out_sector.clear();
        out_layer.clear();
        out_component.clear();
        out_computed_time.clear();
        out_reco_time.clear();
        out_bar_z.clear();

        // Build lookup for reco hits: key=(s,l,c) -> list of (time, index)
        std::map<int, std::vector<std::pair<double, int>>> recoMap;
        for (size_t i = 0; i < sector->size(); i++) {
            int key = (*sector)[i] * 1000 + (*layer)[i] * 100 + (*component)[i];
            recoMap[key].push_back({(*time_v)[i], (int)i});
        }

        // ---- Process wedge TDC hits ----
        for (size_t i = 0; i < tdc_sector->size(); i++) {
            int s = (*tdc_sector)[i];
            int l = (*tdc_layer)[i];
            int c = (*tdc_component)[i];
            double tdcVal = (*tdc)[i];

            if (c >= 10) continue;  // skip bars here

            TimeOffset offset = constants.getTimeOffset(s, l, c);
            double computed = wedgeTime(tdcVal, starttime, offset);

            // Find matching reco hit
            int recoKey = s * 1000 + l * 100 + c;
            auto it = recoMap.find(recoKey);
            if (it == recoMap.end()) {
                nWedgeUnmatched++;
                continue;
            }

            // Match to closest reco time
            double bestDiff = 1e9;
            int bestIdx = -1;
            for (auto& [rt, ri] : it->second) {
                double diff = std::abs(computed - rt);
                if (diff < bestDiff) {
                    bestDiff = diff;
                    bestIdx = ri;
                }
            }

            if (bestIdx >= 0) {
                double recoTime = (*time_v)[bestIdx];
                double residual = computed - recoTime;

                h_res_wedge->Fill(residual);
                h_corr_wedge->Fill(recoTime, computed);
                getResHist(s, l, c)->Fill(residual);

                out_sector.push_back(s);
                out_layer.push_back(l);
                out_component.push_back(c);
                out_computed_time.push_back(computed);
                out_reco_time.push_back(recoTime);
                out_bar_z.push_back(0.0);

                nWedgeMatched++;
            }
        }

        // ---- Process bar TDC hits ----
        // Group by (sector, layer): collect order 0 and order 1 entries
        // key = sector*10 + layer
        std::map<int, std::vector<BarTDCHit>> barDown, barUp;
        for (size_t i = 0; i < tdc_sector->size(); i++) {
            if ((*tdc_component)[i] != 10) continue;

            int s = (*tdc_sector)[i];
            int l = (*tdc_layer)[i];
            int o = (*tdc_order)[i];
            int key = s * 10 + l;

            BarTDCHit hit{(*tdc)[i], (*tot)[i]};
            if (o == 0) barDown[key].push_back(hit);
            else        barUp[key].push_back(hit);
        }

        // Match bar pairs
        for (auto& [slKey, downs] : barDown) {
            int s = slKey / 10;
            int l = slKey % 10;

            auto itUp = barUp.find(slKey);
            if (itUp == barUp.end()) continue;

            TimeOffset offset = constants.getTimeOffset(s, l, 10);
            double veff_ccdb = constants.getVeff(s, l);
            double timeShift = (starttime < 0) ? ATOFParam::FT_TIME_SHIFT : 0.0;

            for (auto& dHit : downs) {
                double tDown = barDownTime(dHit.tdc, starttime, offset);

                for (auto& uHit : itUp->second) {
                    double tUp = barUpTime(uHit.tdc, starttime, offset);

                    // Apply time window cut
                    if (std::abs(tUp + tDown - timeShift) >= ATOFParam::BAR_TIME_WINDOW)
                        continue;

                    double computed = barTime(tUp, tDown, uHit.tot, dHit.tot, veff_ccdb);
                    double z = barZ(tUp, tDown, veff_ccdb);

                    // Find matching reco bar hit
                    int recoKey = s * 1000 + l * 100 + 10;
                    auto it = recoMap.find(recoKey);
                    if (it == recoMap.end()) {
                        nBarUnmatched++;
                        continue;
                    }

                    double bestDiff = 1e9;
                    int bestIdx = -1;
                    for (auto& [rt, ri] : it->second) {
                        double diff = std::abs(computed - rt);
                        if (diff < bestDiff) {
                            bestDiff = diff;
                            bestIdx = ri;
                        }
                    }

                    if (bestIdx >= 0) {
                        double recoTime = (*time_v)[bestIdx];
                        double residual = computed - recoTime;

                        h_res_bar->Fill(residual);
                        h_corr_bar->Fill(recoTime, computed);
                        getResHist(s, l, 10)->Fill(residual);

                        out_sector.push_back(s);
                        out_layer.push_back(l);
                        out_component.push_back(10);
                        out_computed_time.push_back(computed);
                        out_reco_time.push_back(recoTime);
                        out_bar_z.push_back(z);

                        nBarMatched++;
                    } else {
                        nBarUnmatched++;
                    }
                }
            }
        }

        outTree->Fill();
    }

    // Print summary
    std::cout << "\n=== Validation Summary ===" << std::endl;
    std::cout << "Wedge hits matched: " << nWedgeMatched
              << "  unmatched: " << nWedgeUnmatched << std::endl;
    std::cout << "Bar hits matched:   " << nBarMatched
              << "  unmatched: " << nBarUnmatched << std::endl;

    if (h_res_wedge->GetEntries() > 0) {
        std::cout << "Wedge residual mean: " << h_res_wedge->GetMean()
                  << " ns  RMS: " << h_res_wedge->GetRMS() << " ns" << std::endl;
    }
    if (h_res_bar->GetEntries() > 0) {
        std::cout << "Bar residual mean:   " << h_res_bar->GetMean()
                  << " ns  RMS: " << h_res_bar->GetRMS() << " ns" << std::endl;
    }

    // Draw summary plots
    gStyle->SetOptStat(111111);
    // Move stat box to bottom-right
    gStyle->SetStatX(0.88);
    gStyle->SetStatY(0.50);
    gStyle->SetStatW(0.20);
    gStyle->SetStatH(0.15);

    std::string pdfName = plotDir + "/validation_" + std::to_string(runNumber) + ".pdf";

    TCanvas* c1 = new TCanvas("c1", "Validation", 1200, 800);
    c1->Divide(2, 2);

    c1->cd(1);
    h_corr_wedge->Draw("COLZ");
    TLine* line1 = new TLine(-300, -300, 300, 300);
    line1->SetLineColor(kRed);
    line1->SetLineStyle(2);
    line1->Draw("same");

    c1->cd(2);
    h_res_wedge->Draw();

    c1->cd(3);
    h_corr_bar->Draw("COLZ");
    TLine* line2 = new TLine(-300, -300, 300, 300);
    line2->SetLineColor(kRed);
    line2->SetLineStyle(2);
    line2->Draw("same");

    c1->cd(4);
    h_res_bar->Draw();

    c1->SaveAs(pdfName.c_str());

    // Save everything
    fout->cd();
    outTree->Write();
    h_res_wedge->Write();
    h_res_bar->Write();
    h_corr_wedge->Write();
    h_corr_bar->Write();

    // Save per-channel histograms in a subdirectory
    TDirectory* chanDir = fout->mkdir("per_channel");
    chanDir->cd();
    for (auto& [key, h] : h_res_slc) {
        h->Write();
    }

    fout->Close();
    fin->Close();

    std::cout << "\nOutput: " << outName << std::endl;
    std::cout << "Plots:  " << pdfName << std::endl;

    return 0;
}
