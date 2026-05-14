#ifndef CRYSTAL_BALL_FIT_H
#define CRYSTAL_BALL_FIT_H

#include <TH1D.h>
#include <TF1.h>

struct FitResult {
    double constant = 0;  // par[0]
    double mean     = 0;  // par[1]
    double sigma    = 0;  // par[2]
    double alpha    = 0;  // par[3]
    double n        = 0;  // par[4]
    double chi2ndf  = 0;
    int    status   = -1;
    TF1*   func     = nullptr;
};

enum class FitMode { TDC_TIME, TIME };

// Fit a Crystal Ball to the histogram.
// isBar: true = use max bin for peak, false = use TSpectrum
// mode: TDC_TIME or TIME (different fit range and sigma limits)
FitResult fitCrystalBall(TH1D* h, bool isBar, FitMode mode = FitMode::TIME);

#endif
