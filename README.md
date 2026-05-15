# ATOF Timeline and Reconstruction

**Author:** Zhiwan Xu
**Date:** May 14, 2026

## 0. Data Preparation

Input data must be prepared in ROOT format with the required tree structure. For sample code and details, contact the author.

## 1. Build

```bash
make clean && make
```

This produces four executables in `build/`:
- `validation` — Step 1: reconstruction validation
- `timeline` — Step 2: timeline QA
- `slope_calibration` — Step 3: slope calibration
- `reconstruction` — Step 4: updated reconstruction

## 2. Run

### Step 1: Reconstruction Validation

```bash
./build/validation <input.root>
```

### Step 2: Timeline QA

```bash
./build/timeline --batch --start-run <start> --stop-run <end>
```

### Step 3: Slope Calibration

```bash
./build/slope_calibration --start-run <start> --stop-run <end> --ref-run <ref>
```

For sub-periods:

```bash
./build/slope_calibration --start-run <start> --stop-run <end> --ref-run <ref> --split-run
```

### Step 4: Updated Reconstruction

```bash
./build/reconstruction --start-run <start> --stop-run <end>
```

With split points:

```bash
./build/reconstruction --start-run <start> --stop-run <end> --split-run <break1> <break2> --period-start <start> --period-end <end>
```
