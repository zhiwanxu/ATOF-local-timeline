#ifndef ATOF_TIME_H
#define ATOF_TIME_H

#include "atof_constants.h"

// Compute wedge hit time from TDC
// Formula: t = TDC * TDC2TIME - starttime - (WEDGE_THICKNESS/2)/VEFF - t0 - dt
// dt = timeline correction (default 0)
double wedgeTime(double tdc, double starttime, const TimeOffset& offset, double dt = 0.0);

// Compute bar downstream (order=0) time from TDC
// Formula: t = TDC * TDC2TIME - starttime + tud/2 - t0/2 - dt
double barDownTime(double tdc, double starttime, const TimeOffset& offset, double dt = 0.0);

// Compute bar upstream (order=1) time from TDC
// Formula: t = TDC * TDC2TIME - starttime - tud/2 - t0/2 - dt
double barUpTime(double tdc, double starttime, const TimeOffset& offset, double dt = 0.0);

// Compute bar z-position from matched up/down times
// Formula: z = veff_ccdb/2 * (t_up - t_down)
double barZ(double t_up, double t_down, double veff_ccdb);

// Compute final bar time from matched up/down times
// Algebraically equivalent to (t_up + t_down) / 2
// Implements the Java code path: select SiPM by energy, correct by z/veff
double barTime(double t_up, double t_down, double tot_up, double tot_down, double veff_ccdb);

#endif
