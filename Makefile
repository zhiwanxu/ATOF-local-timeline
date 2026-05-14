CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall $(shell root-config --cflags) -Isrc/common -Isrc/timeline
LDFLAGS  = $(shell root-config --libs) -lSpectrum

BUILDDIR = build

COMMON_SRCS = src/common/atof_constants.cc src/common/atof_time.cc
COMMON_OBJS = $(patsubst src/common/%.cc,$(BUILDDIR)/%.o,$(COMMON_SRCS))

TIMELINE_SRCS = src/timeline/crystal_ball_fit.cc
TIMELINE_OBJS = $(patsubst src/timeline/%.cc,$(BUILDDIR)/%.o,$(TIMELINE_SRCS))

all: $(BUILDDIR)/validation $(BUILDDIR)/timeline $(BUILDDIR)/slope_calibration $(BUILDDIR)/reconstruction

$(BUILDDIR)/validation: src/validation/validation.cc $(COMMON_OBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(BUILDDIR)/timeline: src/timeline/timeline.cc $(TIMELINE_OBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(BUILDDIR)/%.o: src/common/%.cc src/common/%.h | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(BUILDDIR)/reconstruction: src/reconstruction/reconstruction.cc $(COMMON_OBJS) | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(BUILDDIR)/slope_calibration: src/calibration/slope_calibration.cc | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(BUILDDIR)/%.o: src/timeline/%.cc src/timeline/%.h | $(BUILDDIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

clean:
	rm -rf $(BUILDDIR)

.PHONY: all clean
