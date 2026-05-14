#include "crystal_ball_fit.h"
#include <TSpectrum.h>
#include <TMath.h>
#include <iostream>
#include <algorithm>
#include <vector>
#include <cmath>

// Find the peak position to seed the Crystal Ball fit.
static double findPeakPosition(TH1D* h, bool isBar) {
    if (isBar) {
        return h->GetBinCenter(h->GetMaximumBin());
    }

    // Wedge: use TSpectrum on a clone
    TH1D* hClone = (TH1D*)h->Clone("_tspec_tmp");
    hClone->SetDirectory(nullptr);

    TSpectrum spec(10);
    int nPeaks = spec.Search(hClone, 2, "", 0.05);
    delete hClone;

    if (nPeaks <= 0) {
        return h->GetBinCenter(h->GetMaximumBin());
    }

    double* xPeaks = spec.GetPositionX();
    double* yPeaks = spec.GetPositionY();

    // Copy peak data and find the highest peak
    std::vector<std::pair<double, double>> peaks;
    double maxAmp = 0;
    double maxPeakX = 0;
    for (int i = 0; i < nPeaks; i++) {
        peaks.push_back({xPeaks[i], yPeaks[i]});
        if (yPeaks[i] > maxAmp) {
            maxAmp = yPeaks[i];
            maxPeakX = xPeaks[i];
        }
    }

    // Sort by x-position (ascending)
    std::sort(peaks.begin(), peaks.end());

    // Find the first peak (leftmost) that satisfies:
    // 1) height > 60% of the highest peak
    // 2) distance from max peak: between -3 and -1 ns (left side, not too close, not too far)
    // 3) must be to the left of the highest peak
    double threshold = 0.6 * maxAmp;
    for (auto& [x, y] : peaks) {
        if (x >= maxPeakX) break;
        double dist = x - maxPeakX;  // negative since x < maxPeakX
        if (y > threshold && dist > -3.0 && dist < -1.0) {
            return x;
        }
    }

    // No qualifying left-side peak found — use the max peak
    return h->GetBinCenter(h->GetMaximumBin());
}

FitResult fitCrystalBall(TH1D* h, bool isBar, FitMode mode) {
    FitResult result;
    if (!h || h->GetEntries() < 50) return result;

    double maxContent = h->GetMaximum();
    if (maxContent <= 0) return result;

    double peakPos = findPeakPosition(h, isBar);
    int peakBin = h->FindBin(peakPos);
    double peakHeight = h->GetBinContent(peakBin);
    if (peakHeight <= 0) return result;

    // Estimate sigma via FWHM
    double halfMax = peakHeight / 2.0;
    int bLow = peakBin, bHigh = peakBin;
    int nBins = h->GetNbinsX();
    while (bLow > 1 && h->GetBinContent(bLow) > halfMax) bLow--;
    while (bHigh < nBins && h->GetBinContent(bHigh) > halfMax) bHigh++;
    double fwhm = h->GetBinCenter(bHigh) - h->GetBinCenter(bLow);
    double sigmaEst = (fwhm > 0) ? fwhm / 2.35 : 0.5;
    if (sigmaEst <= 0) sigmaEst = 0.5;

    // Mode-dependent fit range and sigma limits
    double fitLow, fitHigh, sigmaLo, sigmaHi, meanWindow;
    if (mode == FitMode::TDC_TIME) {
        fitLow    = peakPos - 2.0;
        fitHigh   = peakPos + 1.5;
        sigmaLo   = 0.1;
        sigmaHi   = 2.0;
        meanWindow = 0.4;
    } else {  // TIME
        fitLow    = peakPos - 1.0;
        fitHigh   = peakPos + 1.0;
        sigmaLo   = 0.1;
        sigmaHi   = 1.5;
        meanWindow = 0.4;
    }

    TString fname = TString::Format("cb_%s", h->GetName());
    TF1* cb = new TF1(fname, "crystalball", fitLow, fitHigh);

    cb->SetParameter(0, peakHeight);
    cb->SetParameter(1, peakPos);
    cb->SetParameter(2, sigmaEst);
    cb->SetParameter(3, 1.0);
    cb->SetParameter(4, 2.0);

    // Constant (height): [0.9*peak, 1.1*peak]
    cb->SetParLimits(0, peakHeight * 0.9, peakHeight * 1.1);
    // Mean: within +/- meanWindow of peak position
    cb->SetParLimits(1, peakPos - meanWindow, peakPos + meanWindow);
    // Sigma
    cb->SetParLimits(2, sigmaLo, sigmaHi);
    cb->SetParLimits(3, 0.1, 10.0);
    cb->SetParLimits(4, 1.0, 50.0);

    cb->SetLineColor(kRed);
    cb->SetLineWidth(2);

    int fitStatus = h->Fit(cb, "RQS");

    result.constant = cb->GetParameter(0);
    result.mean     = cb->GetParameter(1);
    result.sigma    = cb->GetParameter(2);
    result.alpha    = cb->GetParameter(3);
    result.n        = cb->GetParameter(4);
    result.chi2ndf  = (cb->GetNDF() > 0) ? cb->GetChisquare() / cb->GetNDF() : 0;
    result.status   = fitStatus;
    result.func     = cb;

    return result;
}
