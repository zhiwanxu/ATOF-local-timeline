#include "crystal_ball_fit.h"

#include <TFile.h>
#include <TKey.h>
#include <TTree.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TApplication.h>
#include <TStyle.h>
#include <TDirectory.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TPDF.h>
#include <TSystem.h>
#include <TPad.h>
#include <TMultiGraph.h>

#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <filesystem>

namespace fs = std::filesystem;

// ---------- Configuration ----------
static const std::string INPUT_DIR      = "/Volumes/Store/ALERT/ifarm/tree/calibration/elastic-tree-v10";
static const std::string LOCAL_RECO_DIR = "output/validation";
static const std::string PLOT_DIR       = "plots/timeline";
static const std::string OUTPUT_DIR     = "output/timeline";
static const std::string FIT_DIR        = "output/fitting_result";

// TDC time = TDC * TDC2TIME (ns)
static const double TDC2TIME     = 0.015625;
static const int    TDCT_NBINS   = 200;
static const double TDCT_LO      = 80.0;
static const double TDCT_HI      = 100.0;

static const int    TIME_NBINS   = 100;
static const double TIME_LO      = -5.0;
static const double TIME_HI      = 5.0;

static const int N_SECTORS = 15;
static const int N_LAYERS  = 4;

// Run period table for grouping
struct RPeriod { int start, end; };
static const std::vector<RPeriod> RUN_PERIODS = {
    {21310,21435},{21436,21611},{21612,21978},{21980,22204},
    {22205,22358},{22359,22693},{22694,22708},{22709,22791},
    {22792,22980},{22981,23015},{23016,23065},
};
static int getRunPeriodIdx(int run) {
    for (size_t i = 0; i < RUN_PERIODS.size(); i++)
        if (run >= RUN_PERIODS[i].start && run <= RUN_PERIODS[i].end) return (int)i;
    return -1;
}
static std::string periodPrefix(const RPeriod& rp) {
    return "runperiod_" + std::to_string(rp.start) + "_" + std::to_string(rp.end) + "_";
}

// 12 colors for (component, order) channels
static const int NCOLORS = 12;
static const int kColors[NCOLORS] = {
    kBlack, kRed, kBlue, kGreen+2, kMagenta, kCyan+1,
    kOrange+1, kViolet+1, kSpring+5, kAzure+7, kPink+1, kTeal+3
};

// Map (component, order) to a color index (0-11)
// c0o0=0, c1o0=1, ..., c9o0=9, c10o0=10, c10o1=11
static int colorIndex(int component, int order) {
    if (component < 10) return component;
    return 10 + order;
}

// Label for a (component, order) channel
static std::string channelLabel(int component, int order) {
    if (component < 10) return "wedge " + std::to_string(component);
    return (order == 0) ? "bar down" : "bar up";
}

// Label for a (component) time channel
static std::string timeChannelLabel(int component) {
    if (component < 10) return "wedge " + std::to_string(component);
    return "bar";
}

// ---------- Key types ----------
struct SLKey {
    int sector, layer;
    bool operator<(const SLKey& o) const {
        return (sector != o.sector) ? sector < o.sector : layer < o.layer;
    }
    std::string label() const {
        return "s" + std::to_string(sector) + "_l" + std::to_string(layer);
    }
    std::string title() const {
        return "Sector " + std::to_string(sector) + " Layer " + std::to_string(layer);
    }
};

struct COKey {  // component, order
    int component, order;
    bool operator<(const COKey& o) const {
        return (component != o.component) ? component < o.component : order < o.order;
    }
    bool isBar() const { return component == 10; }
};

struct CKey {   // component only (for time)
    int component;
    bool operator<(const CKey& o) const { return component < o.component; }
    bool isBar() const { return component == 10; }
};

// Full channel key: (sector, layer, component, order)
struct FullKey {
    int sector, layer, component, order;
    bool operator<(const FullKey& o) const {
        if (sector != o.sector) return sector < o.sector;
        if (layer  != o.layer)  return layer  < o.layer;
        if (component != o.component) return component < o.component;
        return order < o.order;
    }
    bool isBar() const { return component == 10; }
    SLKey sl() const { return {sector, layer}; }
    COKey co() const { return {component, order}; }
};

struct TimeFullKey {
    int sector, layer, component;
    bool operator<(const TimeFullKey& o) const {
        if (sector != o.sector) return sector < o.sector;
        if (layer  != o.layer)  return layer  < o.layer;
        return component < o.component;
    }
    bool isBar() const { return component == 10; }
    SLKey sl() const { return {sector, layer}; }
    CKey  ck() const { return {component}; }
};

// ---------- Per-run data ----------
struct RunData {
    int runNumber;
    // Per (s,l,c,o) tdc_time histograms
    std::map<FullKey, TH1D*> tdctHists;
    std::map<FullKey, FitResult> tdctFits;
    // Per (s,l,c) time histograms
    std::map<TimeFullKey, TH1D*> timeHists;
    std::map<TimeFullKey, FitResult> timeFits;
    // Merged over (s,l): per (c,o) for tdc_time
    std::map<COKey, TH1D*> mergedTdctHists;
    std::map<COKey, FitResult> mergedTdctFits;
    // Merged over (s,l): per (c) for time
    std::map<CKey, TH1D*> mergedTimeHists;
    std::map<CKey, FitResult> mergedTimeFits;
};

// ---------- Utility ----------
static int extractRunNumber(const std::string& filename) {
    auto pos = filename.find("data_");
    if (pos == std::string::npos) return -1;
    return std::stoi(filename.substr(pos + 5));
}

static std::vector<std::string> findRunFiles(const std::string& dir) {
    std::vector<std::string> files;
    for (auto& entry : fs::directory_iterator(dir)) {
        std::string name = entry.path().filename().string();
        if (name.find("data_") == 0 &&
            (name.find("_0_9.root") != std::string::npos ||
             name.find("_0_9_new.root") != std::string::npos))
            files.push_back(entry.path().string());
    }
    std::sort(files.begin(), files.end());
    return files;
}

// ---------- Find saved timeline ROOT files ----------
static std::vector<std::string> findTimelineRootFiles(const std::string& dir) {
    std::vector<std::string> files;
    for (auto& entry : fs::directory_iterator(dir)) {
        std::string name = entry.path().filename().string();
        if (name.find("timeline_run_") == 0 && name.find(".root") != std::string::npos)
            files.push_back(entry.path().string());
    }
    std::sort(files.begin(), files.end());
    return files;
}

static int extractRunFromTimeline(const std::string& filename) {
    // timeline_run_22030.root
    auto pos = filename.find("timeline_run_");
    if (pos == std::string::npos) return -1;
    return std::stoi(filename.substr(pos + 13));
}

// Extract FitResult from a TH1D's attached Crystal Ball function
static FitResult extractFit(TH1D* h) {
    FitResult fr;
    if (!h) return fr;
    TList* funcs = h->GetListOfFunctions();
    if (!funcs || funcs->GetSize() == 0) return fr;
    for (int i = 0; i < funcs->GetSize(); i++) {
        TF1* f = dynamic_cast<TF1*>(funcs->At(i));
        if (f) {
            fr.constant = f->GetParameter(0);
            fr.mean     = f->GetParameter(1);
            fr.sigma    = f->GetParameter(2);
            fr.alpha    = f->GetParameter(3);
            fr.n        = f->GetParameter(4);
            fr.chi2ndf  = (f->GetNDF() > 0) ? f->GetChisquare() / f->GetNDF() : 0;
            fr.status   = 0;  // if function exists, treat as valid
            fr.func     = f;
            break;
        }
    }
    return fr;
}

// Load RunData from a saved timeline ROOT file (plot-only mode)
static RunData loadRunFromROOT(const std::string& filename) {
    RunData rd;
    rd.runNumber = extractRunFromTimeline(filename);

    TFile* f = TFile::Open(filename.c_str(), "READ");
    if (!f || f->IsZombie()) return rd;

    // Load tdc_time histograms
    TDirectory* dTdct = (TDirectory*)f->Get("tdc_time");
    if (dTdct) {
        TIter next(dTdct->GetListOfKeys());
        TKey* key;
        while ((key = (TKey*)next())) {
            TH1D* h = (TH1D*)key->ReadObj();
            h->SetDirectory(nullptr);
            // Parse key from name: h_tdct_rXXXXX_sS_lL_cC_oO
            int s, l, c, o, r;
            if (sscanf(h->GetName(), "h_tdct_r%d_s%d_l%d_c%d_o%d", &r, &s, &l, &c, &o) == 5) {
                FullKey fk{s, l, c, o};
                rd.tdctHists[fk] = h;
                rd.tdctFits[fk] = extractFit(h);
            }
        }
    }

    // Load time histograms
    TDirectory* dTime = (TDirectory*)f->Get("time");
    if (dTime) {
        TIter next(dTime->GetListOfKeys());
        TKey* key;
        while ((key = (TKey*)next())) {
            TH1D* h = (TH1D*)key->ReadObj();
            h->SetDirectory(nullptr);
            int s, l, c, r;
            if (sscanf(h->GetName(), "h_time_r%d_s%d_l%d_c%d", &r, &s, &l, &c) == 4) {
                TimeFullKey tk{s, l, c};
                rd.timeHists[tk] = h;
                rd.timeFits[tk] = extractFit(h);
            }
        }
    }

    // Load merged tdc_time
    TDirectory* dMtdct = (TDirectory*)f->Get("merged_tdc_time");
    if (dMtdct) {
        TIter next(dMtdct->GetListOfKeys());
        TKey* key;
        while ((key = (TKey*)next())) {
            TH1D* h = (TH1D*)key->ReadObj();
            h->SetDirectory(nullptr);
            int c, o, r;
            if (sscanf(h->GetName(), "h_tdct_r%d_merged_c%d_o%d", &r, &c, &o) == 3) {
                COKey ck{c, o};
                rd.mergedTdctHists[ck] = h;
                rd.mergedTdctFits[ck] = extractFit(h);
            }
        }
    }

    // Load merged time
    TDirectory* dMtime = (TDirectory*)f->Get("merged_time");
    if (dMtime) {
        TIter next(dMtime->GetListOfKeys());
        TKey* key;
        while ((key = (TKey*)next())) {
            TH1D* h = (TH1D*)key->ReadObj();
            h->SetDirectory(nullptr);
            int c, r;
            if (sscanf(h->GetName(), "h_time_r%d_merged_c%d", &r, &c) == 2) {
                CKey ck{c};
                rd.mergedTimeHists[ck] = h;
                rd.mergedTimeFits[ck] = extractFit(h);
            }
        }
    }

    f->Close();
    return rd;
}

// ---------- Fill histograms for one run ----------
static RunData fillHistograms(const std::string& inputFile, bool useLocalReco) {
    RunData rd;
    rd.runNumber = extractRunNumber(inputFile);

    TFile* fin = TFile::Open(inputFile.c_str(), "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "Cannot open " << inputFile << std::endl;
        return rd;
    }
    TTree* tree = (TTree*)fin->Get("HIT");
    if (!tree) {
        std::cerr << "ERROR: No HIT tree in " << inputFile << std::endl;
        rd.runNumber = -1;
        fin->Close();
        return rd;
    }

    double starttime;
    std::vector<int>    *sector = nullptr, *layer = nullptr, *component = nullptr;
    std::vector<double> *time_v = nullptr;
    std::vector<int>    *tdc_sector = nullptr, *tdc_layer = nullptr;
    std::vector<int>    *tdc_component = nullptr, *tdc_order = nullptr;
    std::vector<double> *tdc_val = nullptr;

    tree->SetBranchAddress("starttime",     &starttime);
    tree->SetBranchAddress("sector",        &sector);
    tree->SetBranchAddress("layer",         &layer);
    tree->SetBranchAddress("component",     &component);
    tree->SetBranchAddress("time",          &time_v);

    // Check if TDC branches exist
    bool hasTDC = (tree->GetBranch("tdc_sector") != nullptr);
    if (hasTDC) {
        tree->SetBranchAddress("tdc_sector",    &tdc_sector);
        tree->SetBranchAddress("tdc_layer",     &tdc_layer);
        tree->SetBranchAddress("tdc_component", &tdc_component);
        tree->SetBranchAddress("tdc_order",     &tdc_order);
        tree->SetBranchAddress("tdc",           &tdc_val);
    } else {
        std::cerr << "WARNING: run " << rd.runNumber << " missing TDC branches, skipping tdc_time" << std::endl;
    }

    // Local reco source
    TFile* fLR = nullptr;
    TTree* lrTree = nullptr;
    std::vector<int>    *lr_s = nullptr, *lr_l = nullptr, *lr_c = nullptr;
    std::vector<double> *lr_t = nullptr;
    if (useLocalReco) {
        std::string lrFile = LOCAL_RECO_DIR + "/atof_time_" + std::to_string(rd.runNumber) + ".root";
        fLR = TFile::Open(lrFile.c_str(), "READ");
        if (fLR && !fLR->IsZombie()) {
            lrTree = (TTree*)fLR->Get("computed_hits");
            lrTree->SetBranchAddress("sector",        &lr_s);
            lrTree->SetBranchAddress("layer",         &lr_l);
            lrTree->SetBranchAddress("component",     &lr_c);
            lrTree->SetBranchAddress("computed_time", &lr_t);
        } else {
            std::cerr << "WARNING: local reco not found, using input tree" << std::endl;
            useLocalReco = false;
        }
    }

    std::string rstr = std::to_string(rd.runNumber);

    // Histogram creation helpers
    auto mkTdctHist = [&](const std::string& tag) {
        TH1D* h = new TH1D(("h_tdct_r" + rstr + "_" + tag).c_str(),
                            ("TDC Time r" + rstr + " " + tag + ";TDC Time (ns);Entries").c_str(),
                            TDCT_NBINS, TDCT_LO, TDCT_HI);
        h->SetDirectory(nullptr);
        return h;
    };
    auto mkTimeHist = [&](const std::string& tag) {
        TH1D* h = new TH1D(("h_time_r" + rstr + "_" + tag).c_str(),
                            ("Time r" + rstr + " " + tag + ";Time (ns);Entries").c_str(),
                            TIME_NBINS, TIME_LO, TIME_HI);
        h->SetDirectory(nullptr);
        return h;
    };

    auto getTdctHist = [&](const FullKey& k) -> TH1D* {
        auto it = rd.tdctHists.find(k);
        if (it != rd.tdctHists.end()) return it->second;
        std::string tag = "s" + std::to_string(k.sector) + "_l" + std::to_string(k.layer)
                        + "_c" + std::to_string(k.component) + "_o" + std::to_string(k.order);
        TH1D* h = mkTdctHist(tag);
        rd.tdctHists[k] = h;
        return h;
    };
    auto getTimeHist = [&](const TimeFullKey& k) -> TH1D* {
        auto it = rd.timeHists.find(k);
        if (it != rd.timeHists.end()) return it->second;
        std::string tag = "s" + std::to_string(k.sector) + "_l" + std::to_string(k.layer)
                        + "_c" + std::to_string(k.component);
        TH1D* h = mkTimeHist(tag);
        rd.timeHists[k] = h;
        return h;
    };
    auto getMergedTdct = [&](const COKey& k) -> TH1D* {
        auto it = rd.mergedTdctHists.find(k);
        if (it != rd.mergedTdctHists.end()) return it->second;
        std::string tag = "merged_c" + std::to_string(k.component) + "_o" + std::to_string(k.order);
        TH1D* h = mkTdctHist(tag);
        rd.mergedTdctHists[k] = h;
        return h;
    };
    auto getMergedTime = [&](const CKey& k) -> TH1D* {
        auto it = rd.mergedTimeHists.find(k);
        if (it != rd.mergedTimeHists.end()) return it->second;
        std::string tag = "merged_c" + std::to_string(k.component);
        TH1D* h = mkTimeHist(tag);
        rd.mergedTimeHists[k] = h;
        return h;
    };

    long long nEvents = tree->GetEntries();
    std::cout << "  Filling run " << rd.runNumber << " (" << nEvents << " events)..." << std::endl;

    for (long long iEvt = 0; iEvt < nEvents; iEvt++) {
        tree->GetEntry(iEvt);
        if (useLocalReco && lrTree) lrTree->GetEntry(iEvt);

        // TDC time histograms (skip if no TDC branches)
        if (hasTDC) for (size_t i = 0; i < tdc_sector->size(); i++) {
            double tdcTime = (*tdc_val)[i] * TDC2TIME - starttime;
            FullKey fk{(*tdc_sector)[i], (*tdc_layer)[i], (*tdc_component)[i], (*tdc_order)[i]};
            getTdctHist(fk)->Fill(tdcTime);
            getMergedTdct(fk.co())->Fill(tdcTime);
        }

        // Time histograms
        if (useLocalReco && lrTree && lr_s) {
            for (size_t i = 0; i < lr_s->size(); i++) {
                TimeFullKey tk{(*lr_s)[i], (*lr_l)[i], (*lr_c)[i]};
                getTimeHist(tk)->Fill((*lr_t)[i]);
                getMergedTime(tk.ck())->Fill((*lr_t)[i]);
            }
        } else {
            for (size_t i = 0; i < sector->size(); i++) {
                TimeFullKey tk{(*sector)[i], (*layer)[i], (*component)[i]};
                getTimeHist(tk)->Fill((*time_v)[i]);
                getMergedTime(tk.ck())->Fill((*time_v)[i]);
            }
        }
    }

    fin->Close();
    if (fLR) fLR->Close();

    std::cout << "    TDC-time channels: " << rd.tdctHists.size()
              << "  Time channels: " << rd.timeHists.size() << std::endl;
    return rd;
}

// ---------- Fit all histograms in a run ----------
static void fitAllHistograms(RunData& rd) {
    std::cout << "  Fitting run " << rd.runNumber << "..." << std::endl;
    int nGood = 0, nFail = 0;
    for (auto& [k, h] : rd.tdctHists)       { rd.tdctFits[k]       = fitCrystalBall(h, k.isBar(), FitMode::TDC_TIME); (rd.tdctFits[k].status==0 ? nGood : nFail)++; }
    for (auto& [k, h] : rd.timeHists)       { rd.timeFits[k]       = fitCrystalBall(h, k.isBar(), FitMode::TIME);     (rd.timeFits[k].status==0 ? nGood : nFail)++; }
    for (auto& [k, h] : rd.mergedTdctHists) { rd.mergedTdctFits[k] = fitCrystalBall(h, k.isBar(), FitMode::TDC_TIME); (rd.mergedTdctFits[k].status==0 ? nGood : nFail)++; }
    for (auto& [k, h] : rd.mergedTimeHists) { rd.mergedTimeFits[k]  = fitCrystalBall(h, k.isBar(), FitMode::TIME);     (rd.mergedTimeFits[k].status==0 ? nGood : nFail)++; }
    std::cout << "    Fits: " << nGood << " good, " << nFail << " failed" << std::endl;
}

// ---------- Build one timeline TGraphErrors ----------
static TGraphErrors* makeGraph(const std::vector<std::pair<int,FitResult>>& pts,
                                const std::string& name, double xOffset = 0) {
    if (pts.empty()) return nullptr;
    TGraphErrors* g = new TGraphErrors(pts.size());
    g->SetName(name.c_str());
    for (size_t i = 0; i < pts.size(); i++) {
        g->SetPoint(i, pts[i].first + xOffset, pts[i].second.mean);
        g->SetPointError(i, 0, pts[i].second.sigma);
    }
    return g;
}

// ---------- Draw one PDF (one sector/layer or merged, one quantity) ----------
// viewLabel: e.g. "s0_l0" or "merged"
// quantity: "tdc_time" or "time"
static void drawPDF(const std::string& viewLabel, const std::string& viewTitle,
                    const std::string& quantity,
                    const std::vector<RunData>& allRuns,
                    bool isMerged,
                    const std::string& plotDirOverride = "",
                    const std::string& filePrefix = "") {

    bool isTdct = (quantity == "tdc_time");
    int nChannels = isTdct ? 12 : 11;  // 12 for tdc_time (c,o), 11 for time (c)

    // Parse sector/layer from viewLabel if not merged
    int vSector = -1, vLayer = -1;
    if (!isMerged) {
        sscanf(viewLabel.c_str(), "s%d_l%d", &vSector, &vLayer);
    }

    // Build timeline graphs per channel
    TMultiGraph* mg = new TMultiGraph();
    mg->SetTitle((viewTitle + " " + quantity + ";Run Number;CB Mean (" +
                  (isTdct ? "ns" : "ns") + ")").c_str());
    TLegend* leg = new TLegend(0.01, 0.01, 0.99, 0.99);
    leg->SetNColumns(4);
    leg->SetTextSize(0.18);

    // For each channel, collect (run, fitResult) pairs
    for (int ch = 0; ch < nChannels; ch++) {
        int comp, ord;
        if (isTdct) {
            comp = (ch < 10) ? ch : 10;
            ord  = (ch < 10) ? 0  : (ch - 10);
        } else {
            comp = ch;
            ord = 0;
        }

        std::vector<std::pair<int, FitResult>> pts;
        for (auto& rd : allRuns) {
            FitResult fr;
            fr.status = -1;
            if (isTdct) {
                if (isMerged) {
                    auto it = rd.mergedTdctFits.find({comp, ord});
                    if (it != rd.mergedTdctFits.end()) fr = it->second;
                } else {
                    auto it = rd.tdctFits.find({vSector, vLayer, comp, ord});
                    if (it != rd.tdctFits.end()) fr = it->second;
                }
            } else {
                if (isMerged) {
                    auto it = rd.mergedTimeFits.find({comp});
                    if (it != rd.mergedTimeFits.end()) fr = it->second;
                } else {
                    auto it = rd.timeFits.find({vSector, vLayer, comp});
                    if (it != rd.timeFits.end()) fr = it->second;
                }
            }
            // Accept fit if it has a valid function (status may be non-zero but fit is still good)
            if (fr.status >= 0 && fr.sigma > 0) pts.push_back({rd.runNumber, fr});
        }

        std::string gName = "g_" + viewLabel + "_" + quantity + "_ch" + std::to_string(ch);
        double xOffset = ch * 0.05;
        TGraphErrors* g = makeGraph(pts, gName, xOffset);
        if (!g) continue;

        int ci = isTdct ? colorIndex(comp, ord) : comp;
        g->SetMarkerStyle(20);
        g->SetMarkerSize(0.8);
        g->SetMarkerColor(kColors[ci % NCOLORS]);
        g->SetLineColor(kColors[ci % NCOLORS]);
        mg->Add(g, "PE");

        std::string lbl = isTdct ? channelLabel(comp, ord) : timeChannelLabel(comp);
        leg->AddEntry(g, lbl.c_str(), "PE");
    }

    // Create PDF
    std::string usePlotDir = plotDirOverride.empty() ? PLOT_DIR : plotDirOverride;
    std::string pdfName = usePlotDir + "/" + filePrefix + quantity + "_" + viewLabel + ".pdf";
    TCanvas* c = new TCanvas("cPdf", "", 1200, 900);

    c->Print((pdfName + "[").c_str());  // open PDF

    // One page per run
    for (auto& rd : allRuns) {
        c->Clear();

        // Upper pad: timeline
        TPad* pUp = new TPad("pUp", "", 0.0, 0.45, 1.0, 1.0);
        pUp->SetBottomMargin(0.15);
        pUp->SetLeftMargin(0.08);
        pUp->SetRightMargin(0.02);
        pUp->Draw();

        // Legend pad (between upper and lower)
        TPad* pLeg = new TPad("pLeg", "", 0.0, 0.38, 1.0, 0.45);
        pLeg->SetBottomMargin(0);
        pLeg->SetTopMargin(0);
        pLeg->Draw();

        // Lower pad: 3x4 grid of distributions
        TPad* pLow = new TPad("pLow", "", 0.0, 0.0, 1.0, 0.38);
        pLow->SetTopMargin(0.02);
        pLow->Draw();

        // Draw timeline
        pUp->cd();
        if (mg->GetListOfGraphs() && mg->GetListOfGraphs()->GetSize() > 0) {
            mg->Draw("APE");
            mg->GetXaxis()->SetTitle("Run Number");
            mg->GetYaxis()->SetTitle("CB Mean (ns)");
            mg->GetXaxis()->SetTitleSize(0.05);
            mg->GetYaxis()->SetTitleSize(0.05);
            // Fix y-range
            if (isTdct) { mg->GetYaxis()->SetRangeUser(85, 105); }
            else        { mg->GetYaxis()->SetRangeUser(-5, 5);   }

            // Mark current run with a vertical line
            TLine* vline = new TLine(rd.runNumber, mg->GetYaxis()->GetXmin(),
                                     rd.runNumber, mg->GetYaxis()->GetXmax());
            vline->SetLineColor(kGray+1);
            vline->SetLineStyle(2);
            vline->SetLineWidth(2);
            vline->Draw("same");
        }

        // Draw legend
        pLeg->cd();
        leg->Draw();

        // Draw lower pad with distributions
        pLow->cd();
        pLow->Divide(4, 3, 0.002, 0.002);

        for (int ch = 0; ch < nChannels; ch++) {
            pLow->cd(ch + 1);
            gPad->SetLeftMargin(0.12);
            gPad->SetBottomMargin(0.12);

            TH1D* h = nullptr;
            int comp, ord;
            if (isTdct) {
                comp = (ch < 10) ? ch : 10;
                ord  = (ch < 10) ? 0  : (ch - 10);
                if (isMerged) {
                    auto it = rd.mergedTdctHists.find({comp, ord});
                    if (it != rd.mergedTdctHists.end()) h = it->second;
                } else {
                    auto it = rd.tdctHists.find({vSector, vLayer, comp, ord});
                    if (it != rd.tdctHists.end()) h = it->second;
                }
            } else {
                comp = ch;
                ord = 0;
                if (isMerged) {
                    auto it = rd.mergedTimeHists.find({comp});
                    if (it != rd.mergedTimeHists.end()) h = it->second;
                } else {
                    auto it = rd.timeHists.find({vSector, vLayer, comp});
                    if (it != rd.timeHists.end()) h = it->second;
                }
            }

            if (h && h->GetEntries() > 0) {
                int ci = isTdct ? colorIndex(comp, ord) : comp;
                h->SetLineColor(kColors[ci % NCOLORS]);
                h->Draw();
                // Fit function drawn in red (already set in fitCrystalBall)
            } else {
                TLatex* tex = new TLatex(0.3, 0.5, "No data");
                tex->SetNDC();
                tex->SetTextSize(0.1);
                tex->Draw();
            }
        }

        c->Print(pdfName.c_str());
    }

    c->Print((pdfName + "]").c_str());  // close PDF
    delete c;
    delete mg;  // mg owns the graphs
}

// ---------- Main ----------
int main(int argc, char* argv[]) {
    bool useLocalReco  = false;
    bool interactive   = true;
    bool plotOnly      = false;   // --plot-only: read saved ROOT files, skip fill/fit
    bool fullTimeline  = false;   // --full-timeline: combine all periods in one set of PDFs
    std::string inputDir = INPUT_DIR;
    std::string plotDir  = PLOT_DIR;
    std::string outDir   = OUTPUT_DIR;
    std::string fitDir   = FIT_DIR;
    int startRun = 0, stopRun = 99999;

    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--local-reco") useLocalReco = true;
        else if (arg == "--batch") interactive = false;
        else if (arg == "--plot-only") plotOnly = true;
        else if (arg == "--full-timeline") fullTimeline = true;
        else if (arg == "--input-dir" && i + 1 < argc) inputDir = argv[++i];
        else if (arg == "--plot-dir"  && i + 1 < argc) plotDir  = argv[++i];
        else if (arg == "--output-dir"&& i + 1 < argc) outDir   = argv[++i];
        else if (arg == "--fit-dir"   && i + 1 < argc) fitDir   = argv[++i];
        else if (arg == "--start-run" && i + 1 < argc) startRun = std::stoi(argv[++i]);
        else if (arg == "--stop-run"  && i + 1 < argc) stopRun  = std::stoi(argv[++i]);
    }

    TApplication* app = nullptr;
    if (interactive) app = new TApplication("timeline", &argc, argv);

    fs::create_directories(plotDir);

    // ========== Plot-only mode: read saved ROOT files ==========
    if (plotOnly) {
        auto rootFiles = findTimelineRootFiles(outDir);
        std::vector<RunData> allRuns;
        for (auto& rf : rootFiles) {
            int rn = extractRunFromTimeline(rf);
            if (rn < startRun || rn > stopRun) continue;
            std::cout << "Loading " << rf << std::endl;
            RunData rd = loadRunFromROOT(rf);
            if (rd.runNumber > 0) allRuns.push_back(std::move(rd));
        }
        std::sort(allRuns.begin(), allRuns.end(),
                  [](const RunData& a, const RunData& b) { return a.runNumber < b.runNumber; });

        if (allRuns.empty()) {
            std::cerr << "No timeline ROOT files found in " << outDir << std::endl;
            return 1;
        }
        std::cout << "Loaded " << allRuns.size() << " runs for plotting" << std::endl;

        gStyle->SetOptStat(0);
        gStyle->SetOptFit(0);

        if (fullTimeline) {
            // All runs in one set of PDFs, prefix "full_"
            std::string prefix = "full_";
            std::cout << "Generating full timeline PDFs..." << std::endl;
            drawPDF("merged", "All Sectors/Layers", "tdc_time", allRuns, true, plotDir, prefix);
            drawPDF("merged", "All Sectors/Layers", "time",     allRuns, true, plotDir, prefix);
            for (int s = 0; s < N_SECTORS; s++)
                for (int l = 0; l < N_LAYERS; l++) {
                    SLKey sl{s, l};
                    drawPDF(sl.label(), sl.title(), "tdc_time", allRuns, false, plotDir, prefix);
                    drawPDF(sl.label(), sl.title(), "time",     allRuns, false, plotDir, prefix);
                }
        } else {
            // Group by run period
            std::map<int, std::vector<RunData>> periodGroups;
            for (auto& rd : allRuns) {
                int pidx = getRunPeriodIdx(rd.runNumber);
                if (pidx >= 0) periodGroups[pidx].push_back(rd);
            }
            for (auto& [pidx, periodRuns] : periodGroups) {
                const RPeriod& rp = RUN_PERIODS[pidx];
                std::string prefix = periodPrefix(rp);
                std::cout << "Generating PDFs for period " << pidx
                          << " [" << rp.start << "-" << rp.end << "] "
                          << periodRuns.size() << " runs" << std::endl;
                drawPDF("merged", "All Sectors/Layers", "tdc_time", periodRuns, true, plotDir, prefix);
                drawPDF("merged", "All Sectors/Layers", "time",     periodRuns, true, plotDir, prefix);
                for (int s = 0; s < N_SECTORS; s++)
                    for (int l = 0; l < N_LAYERS; l++) {
                        SLKey sl{s, l};
                        drawPDF(sl.label(), sl.title(), "tdc_time", periodRuns, false, plotDir, prefix);
                        drawPDF(sl.label(), sl.title(), "time",     periodRuns, false, plotDir, prefix);
                    }
            }
        }

        std::cout << "PDFs saved to " << plotDir << "/" << std::endl;
        return 0;
    }

    // ========== Normal mode: fill, fit, save, then plot ==========
    auto allFiles = findRunFiles(inputDir);
    std::vector<std::string> runFiles;
    for (auto& f : allFiles) {
        int rn = extractRunNumber(f);
        if (rn >= startRun && rn <= stopRun) runFiles.push_back(f);
    }
    if (runFiles.empty()) {
        std::cerr << "No run files in " << inputDir << " for range [" << startRun << ", " << stopRun << "]" << std::endl;
        return 1;
    }
    std::cout << "Found " << runFiles.size() << " run files in range [" << startRun << ", " << stopRun << "]" << std::endl;

    fs::create_directories(fitDir);
    fs::create_directories(outDir);
    std::vector<RunData> allRuns;
    std::vector<std::string> skippedRuns;
    for (auto& file : runFiles) {
        RunData rd = fillHistograms(file, useLocalReco);
        if (rd.runNumber < 0) {
            skippedRuns.push_back(file + " (no HIT tree)");
            continue;
        }
        if (rd.tdctHists.empty() && rd.timeHists.empty()) {
            skippedRuns.push_back(file + " (no data)");
            continue;
        }
        fitAllHistograms(rd);

        std::string rstr = std::to_string(rd.runNumber);

        // Save ROOT file per run
        {
            std::string rootName = outDir + "/timeline_run_" + rstr + ".root";
            TFile* frun = new TFile(rootName.c_str(), "RECREATE");
            TDirectory* dt = frun->mkdir("tdc_time"); dt->cd();
            for (auto& [k, h] : rd.tdctHists) h->Write();
            TDirectory* dm = frun->mkdir("time"); dm->cd();
            for (auto& [k, h] : rd.timeHists) h->Write();
            TDirectory* dmt = frun->mkdir("merged_tdc_time"); dmt->cd();
            for (auto& [k, h] : rd.mergedTdctHists) h->Write();
            TDirectory* dmm = frun->mkdir("merged_time"); dmm->cd();
            for (auto& [k, h] : rd.mergedTimeHists) h->Write();
            frun->Close();
        }

        // Save tdc_time fitting txt
        {
            std::string fname = fitDir + "/" + rstr + "_tdctime_fitting.txt";
            std::ofstream fout_txt(fname);
            fout_txt << std::fixed << std::setprecision(6);
            for (auto& [k, fr] : rd.tdctFits) {
                fout_txt << k.sector << " " << k.layer << " " << k.component << " " << k.order
                         << " " << fr.constant << " " << fr.mean << " " << fr.sigma
                         << " " << fr.alpha << " " << fr.n << " " << fr.chi2ndf
                         << " " << fr.status << "\n";
            }
        }

        // Save time fitting txt
        {
            std::string fname = fitDir + "/" + rstr + "_time_fitting.txt";
            std::ofstream fout_txt(fname);
            fout_txt << std::fixed << std::setprecision(6);
            for (auto& [k, fr] : rd.timeFits) {
                fout_txt << k.sector << " " << k.layer << " " << k.component
                         << " " << fr.constant << " " << fr.mean << " " << fr.sigma
                         << " " << fr.alpha << " " << fr.n << " " << fr.chi2ndf
                         << " " << fr.status << "\n";
            }
        }

        std::cout << "  Saved: run " << rstr << " (root + txt)" << std::endl;

        allRuns.push_back(std::move(rd));
    }
    std::sort(allRuns.begin(), allRuns.end(),
              [](const RunData& a, const RunData& b) { return a.runNumber < b.runNumber; });

    // Group runs by period
    std::map<int, std::vector<RunData*>> periodGroups;
    for (auto& rd : allRuns) {
        int pidx = getRunPeriodIdx(rd.runNumber);
        if (pidx >= 0) periodGroups[pidx].push_back(&rd);
    }

    // Generate 122 PDFs per run period
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);

    std::cout << "\nGenerating PDFs by run period..." << std::endl;

    for (auto& [pidx, rdPtrs] : periodGroups) {
        const RPeriod& rp = RUN_PERIODS[pidx];
        std::string prefix = periodPrefix(rp);

        // Build a temporary vector of RunData for this period
        std::vector<RunData> periodRuns;
        for (auto* ptr : rdPtrs) periodRuns.push_back(*ptr);

        std::cout << "  Period " << pidx << " [" << rp.start << "-" << rp.end
                  << "] " << periodRuns.size() << " runs" << std::endl;

        // 61 tdc_time + 61 time PDFs
        drawPDF("merged", "All Sectors/Layers", "tdc_time", periodRuns, true, plotDir, prefix);
        drawPDF("merged", "All Sectors/Layers", "time",     periodRuns, true, plotDir, prefix);

        for (int s = 0; s < N_SECTORS; s++) {
            for (int l = 0; l < N_LAYERS; l++) {
                SLKey sl{s, l};
                drawPDF(sl.label(), sl.title(), "tdc_time", periodRuns, false, plotDir, prefix);
                drawPDF(sl.label(), sl.title(), "time",     periodRuns, false, plotDir, prefix);
            }
        }
    }

    std::cout << "PDFs saved to " << plotDir << "/" << std::endl;

    // Interactive mode
    if (interactive && app) {
        std::cout << "\n=== Interactive Mode ===" << std::endl;
        std::cout << "Browse PDFs in " << plotDir << "/" << std::endl;
        std::cout << "Or use: root -l browse_timeline.C" << std::endl;
        app->Run();
    }

    // Print error summary
    if (!skippedRuns.empty()) {
        std::cout << "\n=== Skipped/Error Runs (" << skippedRuns.size() << ") ===" << std::endl;
        for (auto& s : skippedRuns) std::cout << "  " << s << std::endl;
    }
    std::cout << "\nProcessed " << allRuns.size() << " runs successfully, "
              << skippedRuns.size() << " skipped." << std::endl;

    return 0;
}
