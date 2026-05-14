#include <TAxis.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMultiGraph.h>
#include <TPDF.h>
#include <TPad.h>

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <cmath>
#include <filesystem>

namespace fs = std::filesystem;

static const std::string DEF_FIT_DIR  = "output/fitting_result";
static const std::string DEF_OUT_DIR  = "output/calibration";
static const std::string DEF_PLOT_DIR = "plots/calibration";

// These are set from main() args, used by findAvailableRuns
static std::string gFitDir  = DEF_FIT_DIR;

struct RunPeriod { int id, start, end; };
static const std::vector<RunPeriod> RUN_PERIODS = {
    { 0, 21310, 21435}, { 1, 21436, 21611}, { 2, 21612, 21978},
    { 3, 21980, 22204}, { 4, 22205, 22358}, { 5, 22359, 22693},
    { 6, 22694, 22708}, { 7, 22709, 22791}, { 8, 22792, 22980},
    { 9, 22981, 23015}, {10, 23016, 23065},
};

static int getRunPeriodIdx(int runNumber) {
    for (size_t i = 0; i < RUN_PERIODS.size(); i++)
        if (runNumber >= RUN_PERIODS[i].start && runNumber <= RUN_PERIODS[i].end) return (int)i;
    return -1;
}

struct ChKey {
    int sector, layer, component;
    bool operator<(const ChKey& o) const {
        if (sector != o.sector) return sector < o.sector;
        if (layer  != o.layer)  return layer  < o.layer;
        return component < o.component;
    }
};

struct DataPoint { int run; double mean, sigma; };

struct SlopeResult {
    double slope = 0, intercept = 0;
    int ref_run = 0;
    double chi2ndf = 0;
    int status = -1;
};

static const int NCOLORS = 11;
static const int kColors[NCOLORS] = {
    kBlack, kRed, kBlue, kGreen+2, kMagenta, kCyan+1,
    kOrange+1, kViolet+1, kSpring+5, kAzure+7, kPink+1
};

static std::map<ChKey, DataPoint> readTimeFitting(const std::string& filename, int runNumber) {
    std::map<ChKey, DataPoint> result;
    std::ifstream fin(filename);
    if (!fin.is_open()) return result;
    int s, l, c, st;
    double constant, mean, sigma, alpha, n, chi2;
    while (fin >> s >> l >> c >> constant >> mean >> sigma >> alpha >> n >> chi2 >> st)
        result[{s, l, c}] = {runNumber, mean, sigma};
    return result;
}

// Bad runs to skip (known anomalous calibration)
static const std::set<int> BAD_RUNS = {
    21718, 22205, 22320, 22321, 22322, 22359, 22492, 22597, 22603, 22607, 22633, 22874, 22898, 22953, 22957, 23051
};

static std::vector<int> findAvailableRuns() {
    std::vector<int> runs;
    for (auto& entry : fs::directory_iterator(gFitDir)) {
        std::string name = entry.path().filename().string();
        if (name.find("_time_fitting.txt") != std::string::npos)
            runs.push_back(std::stoi(name.substr(0, name.find("_"))));
    }
    std::sort(runs.begin(), runs.end());
    return runs;
}

// Draw one PDF with scatter + fit lines for all (sector, layer) pages
static void drawOnePDF(const std::string& pdfName,
                       const RunPeriod& rp,
                       const std::vector<int>& runs,
                       const std::map<int, std::map<ChKey, DataPoint>>& allData,
                       const std::map<ChKey, SlopeResult>& slopeResults,
                       const std::set<std::pair<int,int>>& slPairs,
                       bool useSigmaErrors,   // true = sigma as error bar, false = 0.02 ns fixed
                       int fixedRefRun)        // -1 = auto, >0 = fixed
{
    TCanvas* c = new TCanvas("cSlope", "", 1200, 800);
    c->Print((pdfName + "[").c_str());

    for (auto& [s, l] : slPairs) {
        c->Clear();
        c->SetLeftMargin(0.10);
        c->SetRightMargin(0.02);
        c->SetBottomMargin(0.12);

        TMultiGraph* mg = new TMultiGraph();
        TString title = TString::Format("Sector %d Layer %d  Period %d-%d;Run Number;Time CB Mean (ns)",
                                        s, l, rp.start, rp.end);
        mg->SetTitle(title);

        TLegend* leg = new TLegend(0.12, 0.70, 0.50, 0.93);
        leg->SetTextSize(0.03);
        bool hasData = false;

        for (int comp = 0; comp <= 10; comp++) {
            ChKey key{s, l, comp};

            std::vector<DataPoint> pts;
            for (int run : runs) {
                auto rit = allData.find(run);
                if (rit == allData.end()) continue;
                auto it = rit->second.find(key);
                if (it != rit->second.end()) pts.push_back(it->second);
            }
            if (pts.empty()) continue;

            TGraphErrors* g = new TGraphErrors(pts.size());
            for (size_t i = 0; i < pts.size(); i++) {
                g->SetPoint(i, pts[i].run + comp * 0.3, pts[i].mean);
                double err = useSigmaErrors ? pts[i].sigma : 0.02;
                g->SetPointError(i, 0, err);
            }

            int ci = comp % NCOLORS;
            g->SetMarkerStyle(20);
            g->SetMarkerSize(0.5);
            g->SetMarkerColor(kColors[ci]);
            g->SetLineColor(kColors[ci]);
            mg->Add(g, "PE");

            std::string lbl = (comp < 10) ? "wedge " + std::to_string(comp) : "bar";
            leg->AddEntry(g, lbl.c_str(), "PE");
            hasData = true;
        }

        if (!hasData) { delete mg; delete leg; continue; }

        mg->Draw("APE");
        mg->GetYaxis()->SetRangeUser(-2, 2);
        mg->GetXaxis()->SetLimits(rp.start, rp.end);

        // Draw fit lines
        for (int comp = 0; comp <= 10; comp++) {
            ChKey key{s, l, comp};
            auto sit = slopeResults.find(key);
            if (sit == slopeResults.end()) continue;

            int ci = comp % NCOLORS;
            TF1* fline = new TF1(TString::Format("fl_%d_%d_%d_%d", s, l, comp, useSigmaErrors),
                                 "pol1", rp.start, rp.end);
            fline->SetParameter(0, sit->second.intercept);
            fline->SetParameter(1, sit->second.slope);
            fline->SetLineColor(kColors[ci]);
            fline->SetLineStyle(2);
            fline->SetLineWidth(2);
            fline->Draw("same");
        }

        leg->Draw();

        // Annotation
        TLatex tex;
        tex.SetNDC();
        tex.SetTextSize(0.025);
        int ypos = 0;
        for (int comp = 0; comp <= 10; comp++) {
            ChKey key{s, l, comp};
            auto sit = slopeResults.find(key);
            if (sit == slopeResults.end()) continue;
            std::string info = (comp < 10 ? "w" + std::to_string(comp) : "bar");
            info += TString::Format(": slope=%.4e ref=%d", sit->second.slope, sit->second.ref_run).Data();
            tex.DrawLatex(0.55, 0.93 - ypos * 0.025, info.c_str());
            ypos++;
        }

        c->Print(pdfName.c_str());
        delete mg;
        delete leg;
    }

    c->Print((pdfName + "]").c_str());
    delete c;
}

// Fit slopes for all channels given data, return results
static std::map<ChKey, SlopeResult> fitSlopes(
    const std::set<ChKey>& allChannels,
    const std::vector<int>& runs,
    const std::map<int, std::map<ChKey, DataPoint>>& allData,
    const RunPeriod& rp,
    bool useSigmaErrors,
    int fixedRefRun)
{
    std::map<ChKey, SlopeResult> results;

    for (auto& key : allChannels) {
        std::vector<DataPoint> pts;
        for (int run : runs) {
            auto rit = allData.find(run);
            if (rit == allData.end()) continue;
            auto it = rit->second.find(key);
            if (it != rit->second.end()) pts.push_back(it->second);
        }
        if (pts.size() < 2) continue;

        TGraphErrors* g = new TGraphErrors(pts.size());
        for (size_t i = 0; i < pts.size(); i++) {
            g->SetPoint(i, pts[i].run, pts[i].mean);
            double err = useSigmaErrors ? pts[i].sigma : 0.02;
            g->SetPointError(i, 0, err);
        }

        TF1* flin = new TF1("flin", "pol1", rp.start, rp.end);
        int fitStatus = g->Fit(flin, "RQS");

        double slope     = flin->GetParameter(1);
        double intercept = flin->GetParameter(0);
        double chi2ndf   = (flin->GetNDF() > 0) ? flin->GetChisquare() / flin->GetNDF() : 0;

        int ref_run;
        if (fixedRefRun > 0) {
            ref_run = fixedRefRun;
        } else {
            ref_run = runs[runs.size() / 2];
            if (std::abs(slope) > 1e-12) {
                double x0 = -intercept / slope;
                double bestDist = 1e9;
                for (int run : runs) {
                    if (std::abs(run - x0) < bestDist) {
                        bestDist = std::abs(run - x0);
                        ref_run = run;
                    }
                }
            }
        }

        results[key] = {slope, intercept, ref_run, chi2ndf, fitStatus};
        delete g;
        delete flin;
    }
    return results;
}

int main(int argc, char* argv[]) {
    int startRun = 0, stopRun = 99999;
    int fixedRefRun = -1;
    bool splitRun = false;
    std::string fitDir  = DEF_FIT_DIR;
    std::string outDir  = DEF_OUT_DIR;
    std::string plotDir = DEF_PLOT_DIR;

    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--start-run" && i + 1 < argc) startRun = std::stoi(argv[++i]);
        else if (arg == "--stop-run" && i + 1 < argc) stopRun = std::stoi(argv[++i]);
        else if (arg == "--ref-run" && i + 1 < argc) fixedRefRun = std::stoi(argv[++i]);
        else if (arg == "--fit-dir" && i + 1 < argc) fitDir = argv[++i];
        else if (arg == "--out-dir" && i + 1 < argc) outDir = argv[++i];
        else if (arg == "--plot-dir" && i + 1 < argc) plotDir = argv[++i];
        else if (arg == "--split-run") splitRun = true;
    }
    gFitDir = fitDir;

    auto foundRuns = findAvailableRuns();
    std::vector<int> allRunNumbers;
    int nSkippedBad = 0;
    for (int r : foundRuns) {
        if (r >= startRun && r <= stopRun) {
            if (BAD_RUNS.count(r)) { nSkippedBad++; continue; }
            allRunNumbers.push_back(r);
        }
    }

    if (allRunNumbers.empty()) {
        std::cerr << "No fitting results in " << fitDir << " for range [" << startRun << ", " << stopRun << "]" << std::endl;
        return 1;
    }
    std::cout << "Found " << allRunNumbers.size() << " runs in range ["
              << startRun << ", " << stopRun << "]";
    if (nSkippedBad > 0) std::cout << " (" << nSkippedBad << " bad runs skipped)";
    std::cout << std::endl;
    if (fixedRefRun > 0)
        std::cout << "Using fixed reference run: " << fixedRefRun << std::endl;

    // Load data
    std::map<int, std::map<ChKey, DataPoint>> allData;
    for (int run : allRunNumbers) {
        std::string fname = fitDir + "/" + std::to_string(run) + "_time_fitting.txt";
        allData[run] = readTimeFitting(fname, run);
        std::cout << "  Run " << run << ": " << allData[run].size() << " channels" << std::endl;
    }

    // Group by period
    // With --split-run: treat startRun-stopRun as a single custom period
    // Without: group by the hardcoded run period table
    struct PeriodGroup {
        int pstart, pend;
        std::vector<int> runs;
    };
    std::vector<PeriodGroup> groups;

    if (splitRun) {
        PeriodGroup pg;
        pg.pstart = startRun;
        pg.pend   = stopRun;
        pg.runs   = allRunNumbers;
        groups.push_back(pg);
        std::cout << "Split-run mode: treating [" << startRun << "-" << stopRun << "] as one period" << std::endl;
    } else {
        std::map<int, std::vector<int>> periodRuns;
        for (int run : allRunNumbers) {
            int pidx = getRunPeriodIdx(run);
            if (pidx >= 0) periodRuns[pidx].push_back(run);
        }
        for (auto& [pidx, runs] : periodRuns) {
            const RunPeriod& rp = RUN_PERIODS[pidx];
            groups.push_back({rp.start, rp.end, runs});
        }
    }

    std::set<ChKey> allChannels;
    for (auto& [run, data] : allData)
        for (auto& [k, _] : data) allChannels.insert(k);

    fs::create_directories(outDir);
    fs::create_directories(plotDir);
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);

    for (auto& grp : groups) {
        auto& runs = grp.runs;
        RunPeriod rp{0, grp.pstart, grp.pend};

        std::cout << "\n=== [" << rp.start << "-" << rp.end << "] "
                  << runs.size() << " runs ===" << std::endl;

        if (runs.size() < 2) {
            std::cout << "  Need at least 2 runs, skipping" << std::endl;
            continue;
        }

        std::string baseName = "runperiod_" + std::to_string(rp.start) + "_" + std::to_string(rp.end);

        // Collect (sector, layer) pairs
        std::set<std::pair<int,int>> slPairs;
        for (auto& key : allChannels) slPairs.insert({key.sector, key.layer});

        // --- PDF 1: with sigma error bars ---
        auto slopesSigma = fitSlopes(allChannels, runs, allData, rp, true, fixedRefRun);

        std::string txtSigma = outDir + "/" + baseName + "_slope_withsigma.txt";
        {
            std::ofstream fout(txtSigma);
            fout << std::fixed << std::setprecision(8);
            for (auto& [key, sr] : slopesSigma)
                fout << key.sector << " " << key.layer << " " << key.component
                     << " " << sr.slope << " " << sr.intercept << " " << sr.ref_run
                     << " " << sr.chi2ndf << " " << sr.status << "\n";
        }
        std::cout << "  Saved: " << txtSigma << std::endl;

        std::string pdfSigma = plotDir + "/" + baseName + "_calibration_fitting_withsigma.pdf";
        drawOnePDF(pdfSigma, rp, runs, allData, slopesSigma, slPairs, true, fixedRefRun);
        std::cout << "  Saved: " << pdfSigma << std::endl;

        // --- PDF 2: with 0.02 ns fixed error (main PDF) ---
        auto slopesFixed = fitSlopes(allChannels, runs, allData, rp, false, fixedRefRun);

        std::string txtFixed = outDir + "/" + baseName + "_slope.txt";
        {
            std::ofstream fout(txtFixed);
            fout << std::fixed << std::setprecision(8);
            for (auto& [key, sr] : slopesFixed)
                fout << key.sector << " " << key.layer << " " << key.component
                     << " " << sr.slope << " " << sr.intercept << " " << sr.ref_run
                     << " " << sr.chi2ndf << " " << sr.status << "\n";
        }
        std::cout << "  Saved: " << txtFixed << std::endl;

        std::string pdfFixed = plotDir + "/" + baseName + "_calibration_fitting.pdf";
        drawOnePDF(pdfFixed, rp, runs, allData, slopesFixed, slPairs, false, fixedRefRun);
        std::cout << "  Saved: " << pdfFixed << std::endl;
    }

    return 0;
}
