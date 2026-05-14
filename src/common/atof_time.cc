#include "atof_time.h"
#include <cmath>

double wedgeTime(double tdc, double starttime, const TimeOffset& offset, double dt) {
    double t = ATOFParam::TDC2TIME * tdc;
    t -= starttime;
    t -= (ATOFParam::WEDGE_THICKNESS / 2.0) / ATOFParam::VEFF;
    t -= offset.t0;
    t -= dt;
    return t;
}

double barDownTime(double tdc, double starttime, const TimeOffset& offset, double dt) {
    double t = ATOFParam::TDC2TIME * tdc;
    t -= starttime;
    t += offset.tud / 2.0;
    t -= offset.t0 / 2.0;
    t -= dt;
    return t;
}

double barUpTime(double tdc, double starttime, const TimeOffset& offset, double dt) {
    double t = ATOFParam::TDC2TIME * tdc;
    t -= starttime;
    t -= offset.tud / 2.0;
    t -= offset.t0 / 2.0;
    t -= dt;
    return t;
}

double barZ(double t_up, double t_down, double veff_ccdb) {
    return veff_ccdb / 2.0 * (t_up - t_down);
}

double barTime(double t_up, double t_down, double tot_up, double tot_down, double veff_ccdb) {
    // Follows Java BarHit.computeTime():
    // 1. Compute z
    double z = barZ(t_up, t_down, veff_ccdb);

    // 2. Select SiPM with higher energy (energy ~ ToT for comparison)
    // E_down = TOT2ENERGY_BAR * tot_down, E_up = TOT2ENERGY_BAR * tot_up
    // Since TOT2ENERGY_BAR is the same factor, just compare tot values
    bool useDownstream = (tot_down > tot_up);

    double sipmTime   = useDownstream ? t_down : t_up;
    double zDirection  = useDownstream ? z : -z;

    return sipmTime + zDirection / veff_ccdb;
    // Note: algebraically this always equals (t_up + t_down) / 2.0
}
